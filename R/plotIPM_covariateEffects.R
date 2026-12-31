#' Plot vital rates as functions of fitted covariates
#'
#' @param MCMC.samples an mcmc.list containing the output of the fitted IPM.
#' @param cov.names character vector of covariate names, one per slope parameter.
#' Use "Year" for the temporal trend.
#' @param slope.names character vector of slope parameter names as monitored in
#' the fitted model (ending in .mH, .mO, .Psi, .rho, or .m0).
#' @param envCov.metadata data frame containing scaling and detrending information
#' for the environmental covariates. Output of assemble_inputData().
#' @param Amax integer. Number of age classes.
#' @param Tmax integer. Number of years in the analysis.
#' @param minYear integer. First year in the analysis.
#' @param RepAgeClass integer. Age class for which to make reproductive predictions,
#' given as years of age (range 1 to Amax-1).
#' @param cov.range numeric vector of length 2 specifying the range of standardized
#' covariate values for predictions (default = c(-2.5, 2.5)).
#' @param cov.ranges named list of covariate-specific ranges overriding cov.range.
#' For "Year", the range is given as calendar years. Default = NULL.
#' @param addMean logical. If TRUE, adds the original covariate mean to the
#' back-transformed deviations from the trend (default = FALSE).
#' @param juv.only character vector of slope parameters fitted for juveniles only.
#' @param cov.labels named character vector of covariate labels (optional).
#' @param time.ref integer. Model year index used for centering the temporal trend.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param combine logical. If TRUE (default), also plots all standardized
#' environmental covariates in a combined figure.
#' @param MortAgeClass integer. Age class for mortality predictions in the
#' combined figure (0 = juvenile, default; 1 = adult).
#' @param rho.shift numeric. Shift in the litter size link function: 1 for
#' log(rho - 1) (default), 0 for log(rho) in earlier model fits.
#'
#' @return character vector of plot names. The plots themselves are saved
#' as pdf's in the subfolder "Plots".
#' @export
#'
#' @examples

plotIPM_covariateEffects <- function(MCMC.samples, cov.names, slope.names,
                                    envCov.metadata, Amax, Tmax, minYear,
                                    RepAgeClass = 2, cov.range = c(-2.5, 2.5),
                                    cov.ranges = NULL, addMean = FALSE,
                                    juv.only = NULL, cov.labels = NULL, time.ref = 12,
                                    CI = 0.95, combine = TRUE, MortAgeClass = 0, rho.shift = 1){
  
  ## Check input arguments
  if(length(rho.shift) != 1 || !is.numeric(rho.shift) || !(rho.shift %in% c(0, 1))){
    stop("rho.shift must be 0 (log(rho)) or 1 (log(rho - 1)).")
  }
  if(length(cov.names) != length(slope.names) | length(slope.names) == 0){
    stop("cov.names and slope.names must have the same non-zero length.")
  }
  if(length(RepAgeClass) != 1 || !(RepAgeClass %in% 1:(Amax-1))){
    stop("RepAgeClass must be specified as years of age (range 1 to Amax-1).")
  }
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  
  if(!is.logical(addMean) || length(addMean) != 1 || is.na(addMean)){
    stop("addMean must be TRUE or FALSE.")
  }
  
  if(length(MortAgeClass) != 1 || !(MortAgeClass %in% c(0, 1))){
    stop("MortAgeClass must be 0 (juvenile) or 1 (adult).")
  }
  
  ## Identify vital rates based on slope parameter names
  param.names <- sub(".*\\.", "", slope.names)
  if(any(!(param.names %in% c("mH", "mO", "Psi", "rho", "m0")))){
    stop("Unsupported vital rate in slope.names.")
  }
  
  ## Check if covariate metadata is available
  meta.names <- c("detrended_mean", "detrended_sd")
  if(addMean){meta.names <- c(meta.names, "original_mean")}
  if(any(cov.names != "Year")){
    if(is.null(envCov.metadata) ||
       !all(c("covariate", meta.names) %in% names(envCov.metadata)) ||
       !all(unique(cov.names[cov.names != "Year"]) %in% envCov.metadata$covariate)){
      stop("Covariate metadata missing. Reassemble the input data used to fit this model with the updated assemble_inputData().")
    }
  }
  
  ## Create plot folder if not present
  if(!dir.exists("Plots")){dir.create("Plots")}
  
  #----------------------------#
  # Make covariate predictions #
  #----------------------------#
  
  ## Convert MCMC samples to matrix
  out.mat <- as.matrix(MCMC.samples)
  
  ## Set quantiles for posterior summaries
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Set up empty dataframe to store results
  covPred.data <- data.frame()
  
  ## List all covariate-vital rate combinations (incl. effects not fitted)
  effect.data <- expand.grid(Covariate = unique(cov.names),
                              ParamName = unique(param.names),
                              stringsAsFactors = FALSE) %>%
    dplyr::left_join(data.frame(Covariate = cov.names, ParamName = param.names,
                                Slope = slope.names), by = c("Covariate", "ParamName"))
  
  ## Make posterior predictions for covariate effects
  for(p in 1:nrow(effect.data)){
    
    # Select covariate and corresponding slope parameter
    cov.name <- effect.data$Covariate[p]
    param.name <- effect.data$ParamName[p]
    slope.name <- effect.data$Slope[p]
    
    # Make vector of covariate values for which to predict
    if(cov.name == "Year"){
      cov.range.temp <- c(minYear, minYear + Tmax - 1 - as.integer(param.name %in% c("mH", "mO")))
    }else{
      cov.range.temp <- cov.range
    }
    if(!is.null(cov.ranges[[cov.name]])){
      cov.range.temp <- cov.ranges[[cov.name]]
      if(cov.name == "Year" & param.name %in% c("mH", "mO")){
        cov.range.temp[2] <- min(cov.range.temp[2], minYear + Tmax - 2)
      }
    }
    if(length(cov.range.temp) != 2 || any(!is.finite(cov.range.temp)) ||
       cov.range.temp[2] <= cov.range.temp[1]){
      stop(paste0("Invalid prediction range for ", cov.name, "."))
    }
    cov <- seq(cov.range.temp[1], cov.range.temp[2], length.out = 100)
    
    # Back-transform environmental covariates (deviations from trend)
    if(cov.name == "Year"){
      cov.orig <- cov
      cov <- cov - minYear + 1 - time.ref
    }else{
      cov.meta <- subset(envCov.metadata, covariate == cov.name)
      if(nrow(cov.meta) != 1 || any(!is.finite(unlist(cov.meta[, meta.names]))) ||
         cov.meta$detrended_sd <= 0){
        stop(paste0("Invalid covariate metadata for ", cov.name, "."))
      }
      cov.orig <- cov*cov.meta$detrended_sd + cov.meta$detrended_mean
      if(addMean){cov.orig <- cov.orig + cov.meta$original_mean}
    }
    
    # Set age classes for prediction
    if(param.name %in% c("mH", "mO")){
      AgeClasses <- c(0, 1)
    }else if(param.name %in% c("Psi", "rho")){
      AgeClasses <- RepAgeClass
    }else{
      AgeClasses <- NA
    }
    
    for(a in AgeClasses){
      
      # Set slope to 0 for effects not fitted (incl. age-specific effects)
      fitted <- !is.na(slope.name) && !(slope.name %in% juv.only & !is.na(a) & a != 0)
      beta <- if(fitted) out.mat[, slope.name] else 0
      
      for(x in 1:length(cov)){
        
        # Pregnancy rate
        if(param.name == "Psi"){
          pred <- out.mat[, "par.a"]*plogis(out.mat[, "par.b"]*(out.mat[, "par.c"] - (a+1)) +
                                            beta*cov[x])
        }
        
        # Fetus number
        if(param.name == "rho"){
          pred <- rho.shift + exp(log(out.mat[, "mean.rho"]-rho.shift) + out.mat[, "a.eff1"]*(a+1) +
                        beta*cov[x])
        }
        
        # Harvest and natural mortality
        if(param.name %in% c("mH", "mO")){
          pred <- exp(log(out.mat[, paste0("Mu.", param.name, "[", a+1, "]")]) +
                        beta*cov[x])
        }
        
        # Denning survival
        if(param.name == "m0"){
          m0 <- exp(log(-log(out.mat[, "Mu.S0"])) + beta*cov[x])
          pred <- exp(-m0)
        }
        
        # Assemble in temporary data frame
        data.temp <- data.frame(Covariate = cov.name,
                                CovValue = cov[x],
                                CovValue_orig = cov.orig[x],
                                ParamName = param.name,
                                Age = a,
                                Fitted = fitted,
                                lCI = unname(quantile(pred, probs = probs[1])),
                                median = median(pred),
                                uCI = unname(quantile(pred, probs = probs[3])))
        
        # Combine in main data frame
        covPred.data <- rbind(covPred.data, data.temp)
      }
    }
  }
  
  ## Add labels and arrange factor levels
  age.lab <- ifelse(RepAgeClass == Amax-1, paste0(RepAgeClass, "+"), RepAgeClass)
  VR.labs <- c("Harvest mortality (juvenile)", "Harvest mortality (adult)",
               "Natural mortality (juvenile)", "Natural mortality (adult)",
               paste0("Pregnancy rate (age ", age.lab, ")"),
               paste0("Fetus number (age ", age.lab, ")"), "Denning survival")
  
  covPred.data <- covPred.data %>%
    dplyr::mutate(VitalRate = dplyr::case_when(ParamName == "mH" & Age == 0 ~ VR.labs[1],
                                              ParamName == "mH" & Age == 1 ~ VR.labs[2],
                                              ParamName == "mO" & Age == 0 ~ VR.labs[3],
                                              ParamName == "mO" & Age == 1 ~ VR.labs[4],
                                              ParamName == "Psi" ~ VR.labs[5],
                                              ParamName == "rho" ~ VR.labs[6],
                                              ParamName == "m0" ~ VR.labs[7]),
                  VitalRate = factor(VitalRate, levels = VR.labs))
  
  ## Define labels and plot colors for individual covariate effects
  VR.labs.ind <- c("Harvest mortality", "Natural mortality", VR.labs[5:7])
  plot.colors <- c("#005F94FF", "#089392FF", "#52BA88FF", "#BED68AFF", "#047993FF", "grey65")
  names(plot.colors) <- c(VR.labs.ind, "Not fitted")
  plot.fills <- plot.colors
  plot.fills["Not fitted"] <- "grey85"
  
  #----------------------------#
  # Plot covariate predictions #
  #----------------------------#
  
  ## Individual covariate effects (original units)
  plotList <- c()
  for(cov.name in unique(cov.names)){
    
    cov.lab <- if(cov.name %in% names(cov.labels)) unname(cov.labels[cov.name]) else cov.name
    if(cov.name != "Year"){
      cov.lab <- paste0(cov.lab, if(addMean) "\n(Deviation from trend + original mean)" else "\n(Deviation from trend)")
    }
    
    # Combine juvenile and adult mortality in a single panel
    covPred.temp <- covPred.data %>%
      dplyr::filter(Covariate == cov.name) %>%
      dplyr::mutate(VitalRate = dplyr::case_when(ParamName == "mH" ~ VR.labs.ind[1],
                                                ParamName == "mO" ~ VR.labs.ind[2],
                                                TRUE ~ as.character(VitalRate)),
                    VitalRate = factor(VitalRate, levels = VR.labs.ind),
                    LifeStage = dplyr::case_when(ParamName %in% c("mH", "mO") & Age == 0 ~ "Juvenile",
                                                ParamName %in% c("mH", "mO") & Age == 1 ~ "Adult",
                                                TRUE ~ "Other"),
                    PlotGroup = ifelse(Fitted, as.character(VitalRate), "Not fitted"))
    
    p.VRs <- ggplot(covPred.temp, aes(x = CovValue_orig, group = LifeStage)) +
      geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = PlotGroup), color = NA, alpha = 0.5) +
      geom_line(data = subset(covPred.temp, LifeStage == "Other"),
                aes(y = median, color = PlotGroup)) +
      geom_line(data = subset(covPred.temp, LifeStage != "Other"),
                aes(y = median, color = PlotGroup, linetype = LifeStage)) +
      scale_color_manual(values = plot.colors, guide = "none") +
      scale_fill_manual(values = plot.fills, guide = "none") +
      scale_linetype_manual(name = "Life stage", values = c(Adult = "solid", Juvenile = "dashed")) +
      ylab("Predicted value") + xlab(cov.lab) +
      facet_wrap(~VitalRate, ncol = 2, scales = "free") +
      theme_bw() + theme(panel.grid = element_blank(),
                         legend.position = "inside",
                         legend.position.inside = c(0.45, 0.95),
                         legend.justification = c(1, 1),
                         legend.direction = "vertical",
                         legend.title = element_blank(),
                         legend.text = element_text(size = 8),
                         legend.background = element_blank(),
                         legend.key = element_blank())
    
    if(any(!covPred.temp$Fitted)){
      p.VRs <- p.VRs + labs(caption = "Grey curves: covariate effect not fitted (slope = 0).")
    }
    
    plotName <- paste0("Plots/EnvCovEff_", cov.name, "_VitalRates.pdf")
    pdf(plotName, width = 8, height = 7)
    print(p.VRs)
    dev.off()
    plotList <- c(plotList, plotName)
  }
  
  ## Combined environmental covariate effects (standardized scale)
  covPred.comb <- covPred.data %>%
    dplyr::filter(Covariate != "Year" & Fitted) %>%
    dplyr::filter(!(ParamName %in% c("mH", "mO")) | Age == MortAgeClass)
  
  if(combine & length(unique(covPred.comb$Covariate)) > 1){
    
    cov.names.env <- unique(covPred.comb$Covariate)
    cov.labs.env <- cov.names.env
    if(!is.null(cov.labels)){
      cov.labs.env[cov.names.env %in% names(cov.labels)] <- unname(cov.labels[cov.names.env[cov.names.env %in% names(cov.labels)]])
    }
    plot.colors.cov <- viridis::cividis(length(unique(cov.names[cov.names != "Year"])))
    names(plot.colors.cov) <- unique(cov.names[cov.names != "Year"])
    
    p.VRs_comb <- covPred.comb %>%
      dplyr::mutate(Covariate = factor(Covariate, levels = cov.names.env)) %>%
      ggplot(aes(x = CovValue, group = Covariate)) +
      geom_line(aes(y = median, color = Covariate, linetype = Covariate)) +
      geom_ribbon(aes(ymin = lCI, ymax = uCI, fill = Covariate), color = NA, alpha = 0.3) +
      scale_color_manual(values = plot.colors.cov, labels = cov.labs.env, breaks = cov.names.env) +
      scale_fill_manual(values = plot.colors.cov, labels = cov.labs.env, breaks = cov.names.env) +
      scale_linetype_discrete(labels = cov.labs.env, breaks = cov.names.env) +
      ylab("Predicted value") + xlab("Standardized covariate value") +
      facet_wrap(~VitalRate, ncol = 2, scales = "free_y") +
      theme_bw() + theme(panel.grid = element_blank(), legend.position = "bottom")
    
    plotName <- "Plots/EnvCovEff_VitalRates.pdf"
    pdf(plotName, width = 8, height = 7)
    print(p.VRs_comb)
    dev.off()
    plotList <- c(plotList, plotName)
  }
  
  ## Return list of plots
  return(plotList)
}
