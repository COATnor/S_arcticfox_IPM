#' Compare a number of different models
#'
#' @param Amax integer. Number of age classes to consider in analyses.
#' @param Tmax integer. The number of years to consider in analyses.
#' @param minYear integer. First year to consider in analyses.
#' @param maxYear integer. Last year to display in the time series plots. If not 
#' provided, defaults to minYear+Tmax-1.
#' @param logN logical. If TRUE, plots population size at the log scale. If 
#' FALSE (default), plots population size on the natural scale. 
#' @param post.filepaths character vectors containing paths to .rds files 
#' containing posterior samples from models to compare. Can be provided instead
#' of post.list. 
#' @param post.list list containing posterior samples from models to compare
#' in mcmc.list format. Can be procided instead of post.filepaths. 
#' @param model.names character vector with user-defined names for models to 
#' compare. 
#' @param model.versions character vector indicating the model version: "old"
#' (original 2021 IPM), "new" (updated IPM before correcting the litter size
#' likelihood), or "ztp" (updated IPM with zero-truncated Poisson likelihood
#' and log(rho - 1) predictor, default).
#' @param imm.versions character vector identifying the immigration
#' parameterization of each model: "standardized" (default for current fits),
#' "truncnormal_legacy", "lognormal_legacy", or "normal_legacy"
#' (default for model.versions = "old"). Specify explicitly for earlier
#' updated IPM fits, including ZTP fits made before immigration standardization.
#' @param plotFolder character string containing the path to the folder in which
#' to store comparison plots.  
#' @param returnSumData logical. If TRUE, returns a data frame containing 
#' posterior samples for all compared model as an object into the R workspace. 
#' If FALSE (default), no data is returned.
#'
#' @details Litter size at reference conditions is calculated on the natural
#' scale for each model version. Litter size coefficients and residual SDs
#' are retained on their fitted predictor scale and plotted in separate panels
#' when comparing models with different litter size link functions.
#' Immigration parameters are standardized by posterior draw using
#' standardizeImmigrationParameters(), independently of model.versions.
#' The original untruncated Normal model retains its natural-scale parameters;
#' these pertain to a distribution that can produce negative intensities.
#'
#' @return a dataframe of posterior summaries from all compared models, provided
#' that returnSumData is set to TRUE. The rho.scale column identifies the scale
#' of the litter size effects and residual SD. The imm.version column identifies
#' the input immigration parameterization.
#' @export
#'
#' @examples
#' 
compareModels <- function(Amax, Tmax, minYear, maxYear, logN = FALSE, 
                          post.filepaths, post.list, 
                          model.names,
                          plotFolder, returnSumData = FALSE,
                          model.versions = rep("ztp", length(model.names)),
                          imm.versions = ifelse(model.versions == "old", "normal_legacy", "standardized")){
  
  ## Check models are specified correctly
  if((missing(post.filepaths) & missing(post.list)) |
     (missing(post.filepaths) & missing(post.list))){
    stop("Models have to be specified either via file paths (post.filepaths) or 
         using object names (post.objects).")
  }
  
  ## Make plotting directory if it does not exist already
  if(!dir.exists(plotFolder)){
    dir.create(plotFolder)
  }
  
  ## Count number of models
  nModels <- length(model.names)
  
  if(length(model.versions) != nModels | !all(model.versions %in% c("old", "new", "ztp"))){
    stop("model.versions must contain one 'old', 'new', or 'ztp' value per model.")
  }
  
  ## Identify immigration parameterization
  if(missing(imm.versions) && any(model.versions == "new")){
    stop("Specify imm.versions explicitly for earlier updated IPM fits.")
  }
  if(length(imm.versions) != nModels | !all(imm.versions %in% c("standardized", "truncnormal_legacy",
                                                              "lognormal_legacy", "normal_legacy"))){
    stop("Specify one supported imm.versions value per model.")
  }
  imm.versions <- setNames(imm.versions, model.names)
  
  ## Identify scale of litter size predictor
  if(anyDuplicated(model.names)){
    stop("Model names must be unique.")
  }
  rho.shift <- ifelse(model.versions == "ztp", 1, 0)
  rho.scales <- setNames(ifelse(rho.shift == 1, "log(rho - 1)", "log(rho)"), model.names)
  
  ## Set maxYear if not provided
  if(missing(maxYear)){
    maxYear <- minYear + Tmax - 1
  }
  
  ## Reformat posterior samples
  post.data <- data.frame()
  for(i in 1:nModels){
    
    # Extract samples for relevant model
    if(!missing(post.list)){
      samples <- as.matrix(post.list[[i]])
    }else{
      samples <- as.matrix(readRDS(post.filepaths[i]))
    }
    
    # Match parameter names and age-class indices from the old model to the new model
    if(model.versions[i] == "old"){
      colnames(samples)[colnames(samples) == "S0"] <- "Mu.S0"
      colnames(samples) <- sub("^S0t\\[", "S0[", colnames(samples))
      
      for(par in c("S", "mH", "mO", "h", "alpha", "Mu.mH", "Mu.mO")){
        old.cols <- grep(paste0("^", gsub(".", "\\.", par, fixed = TRUE), "\\["), colnames(samples))
        if(length(old.cols) > 0){
          old.names <- colnames(samples)[old.cols]
          old.age <- as.numeric(sub("^[^[]+\\[([0-9]+).*", "\\1", old.names))
          
          for(a in 1:Amax){
            idx <- which(old.age == ifelse(a == 1, 2, 1))
            new.samples <- samples[, old.cols[idx], drop = FALSE]
            colnames(new.samples) <- sub("\\[[12]", paste0("[", a), old.names[idx])
            samples <- cbind(samples, new.samples)
          }
          samples <- samples[, -old.cols, drop = FALSE]
        }
      }
    }
    
    # Calculate age-specific litter size at reference conditions
    if(all(c("mean.rho", "a.eff1") %in% colnames(samples))){
      for(a in 2:Amax){
        param.name <- paste0("Mu.rho[", a, "]")
        Mu.rho <- rho.shift[i] + exp(log(samples[, "mean.rho"]-rho.shift[i]) + samples[, "a.eff1"]*a)
        if(param.name %in% colnames(samples)){
          samples[, param.name] <- Mu.rho
        }else{
          samples <- cbind(samples, Mu.rho)
          colnames(samples)[ncol(samples)] <- param.name
        }
      }
    }
    
    # Standardize immigration distribution parameters
    samples <- standardizeParams_Imm(MCMC.samples = samples,
                                     imm.version = imm.versions[i])
    
    # Change format and add to list
    model.data <- reshape2::melt(samples)
    colnames(model.data) <- c("Sample", "Parameter", "Value")
    model.data$Model <- model.names[i]
    post.data <- rbind(post.data, model.data)
  }
  
  ## Summarize posterior samples into median + 95% CI
  sum.data <- post.data %>%
    
    dplyr::group_by(Parameter, Model) %>%
    
    dplyr::summarise(median = median(Value, na.rm = TRUE),
                     lCI = quantile(Value, probs = 0.025, na.rm = TRUE),
                     uCI = quantile(Value, probs = 0.975, na.rm = TRUE),
                     .groups = "keep") %>%
    
    dplyr::mutate(Parameter = as.character(Parameter)) %>%
    
    dplyr::ungroup()
  
  ## Extract and add age and year information
  idx.data <- data.frame(cbind(unique(sum.data$Parameter), stringr::str_extract_all(unique(sum.data$Parameter), pattern = "\\d+", simplify = TRUE))) %>%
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
  
  
  sum.data <- sum.data %>%
    dplyr::left_join(idx.data, by = "Parameter") %>%
    dplyr::mutate(rho.scale = ifelse(ParamName %in% c("a.eff1", "sigma.rho", "epsilon.rho") |
                                      grepl("^beta.*\\.rho$", ParamName), unname(rho.scales[as.character(Model)]), NA_character_),
                  imm.version = unname(imm.versions[as.character(Model)]))
  
  ## Set parameter groups for plotting posterior density overlaps
  plot.params <- list(
    VRmeans = c(paste0("Mu.mH[", 1:Amax, "]"),
                paste0("Mu.mO[", 1:Amax, "]"), 
                paste0("Mu.Psi[", 2:Amax, "]"), 
                paste0("Mu.rho[", 2:Amax, "]"), 
                "par.a", "par.b", "par.c", 
                "mean.rho", "a.eff1",
                "Mu.S0", "avgImm"),
    
    VReffects = c("sigma.mH", "sigma.mO", 
                  "sigma.Psi", "sigma.rho", 
                  "sigma.m0", "sigma.Imm",
                  "betaHP.mH", 
                  "betaR.Psi", "betaY.Psi", "betaRC.Psi", "betaSI.Psi",
                  "betaRC.rho", "betaSI.rho", "betaY.rho",
                  "betaRC.m0", "betaSI.m0", "betaY.m0",
                  "betaY.mO", "betaRC.mO", "betaG.mO", "betaSI.mO"
    ),
    
    Imm = paste0("Imm[", 1:Tmax, "]"),
    
    Ntot = paste0("N.tot[", 1:Tmax, "]"),
    
    Btot = paste0("B.tot[", 1:Tmax, "]"),
    
    Rtot = paste0("R.tot[", 1:Tmax, "]")
  )
  
  ## Set parameters plotting time series of posterior summaries
  plotTS.paramsAge <- list(
    ParamNames = c("S", "mO", "mH", "Psi", "rho"),
    ParamLabels = c("Survival", "Natural mortality", 
                    "Harvest mortality", "Pregnancy rate", "# fetuses/female")
  )
  
  plotTS.params <- list(
    ParamNames = c("N.tot", "B.tot", "R.tot", "m0t", "Imm"),
    ParamLabels = c("Female population size", "# breeding females", "# female recruits", 
                    "Denning mortality", "# female immigrants")
  )
  
  ## Optional: convert population size estimates to log scale
  if(logN){
    
    ## Entire posterior samples
    popN.params <- c(plot.params$Imm, plot.params$Ntot, plot.params$Btot, plot.params$Rtot)
    
    for(i in 1:length(popN.params)){
      post.data$Value[which(post.data$Parameter == popN.params[i])] <- log(post.data$Value[which(post.data$Parameter == popN.params[i])])
    }
    post.data$Value[which(post.data$Value == -Inf)] <- 0
    
    ## Summaries
    popN.rows <- which(sum.data$ParamName %in% c("Imm", "N", "N.tot", "B", "B.tot", "R", "R.tot"))
    sum.data$median[popN.rows] <- ifelse(sum.data$median[popN.rows] == 0, 0, log(sum.data$median[popN.rows]))
    sum.data$lCI[popN.rows] <- ifelse(sum.data$lCI[popN.rows] == 0, 0, log(sum.data$lCI[popN.rows]))
    sum.data$uCI[popN.rows] <- ifelse(sum.data$uCI[popN.rows] == 0, 0, log(sum.data$uCI[popN.rows]))
  }
  
  
  ## Set plotting colors
  plot.cols <- paletteer::paletteer_c("grDevices::Temps", length(model.names))
  
  ## Plot posterior overlaps
  pdf(paste0(plotFolder, "/PosteriorDensities.pdf"), width = 9, height = 6)
  for(x in 1:length(plot.params)){
    
    # Distinguish litter size effects fitted on different predictor scales
    plot.data <- subset(post.data, Parameter %in% plot.params[[x]])
    if(length(unique(rho.shift)) > 1){
      plot.data$Parameter <- as.character(plot.data$Parameter)
      idx <- which(plot.data$Parameter %in% c("a.eff1", "sigma.rho") |
                     grepl("^beta.*\\.rho$", plot.data$Parameter))
      if(length(idx) > 0){
        plot.data$Parameter[idx] <- paste0(plot.data$Parameter[idx], "\n", rho.scales[as.character(plot.data$Model[idx])])
      }
    }
    
    print(
      ggplot(plot.data, aes(x = Value, color = Model, fill = Model)) + 
        geom_density(alpha = 1/nModels) + 
        facet_wrap(~Parameter, scales = "free") + 
        #scale_fill_viridis_d() + scale_color_viridis_d() + 
        scale_fill_manual(values = plot.cols) + scale_color_manual(values = plot.cols) + 
        theme_bw() + theme(panel.grid = element_blank())
    )
  }
  dev.off()
  
  ## Plot posterior summary time series for age-specific parameters
  pdf(paste0(plotFolder, "/PosteriorSummaries_TimeSeriesAge.pdf"), width = 8, height = 8)
  for(x in 1:length(plotTS.paramsAge$ParamNames)){
    
    if(plotTS.paramsAge$ParamNames[x] %in% sum.data$ParamName){
      print(
        ggplot(subset(sum.data, ParamName == plotTS.paramsAge$ParamNames[x] & Year <= maxYear), aes(group = Model)) + 
          geom_line(aes(x = Year, y = median, color = Model)) + 
          geom_ribbon(aes(x = Year, ymin = lCI, ymax = uCI, fill = Model), alpha = 1/nModels) + 
          scale_fill_manual(values = plot.cols) + scale_color_manual(values = plot.cols) + 
          scale_x_continuous(breaks = c(minYear:maxYear), labels = c(minYear:maxYear)) + 
          facet_wrap(~ Age, ncol = 1, scales = "free_y") + 
          ggtitle(plotTS.paramsAge$ParamLabels[x]) +  
          theme_bw() + theme(panel.grid.minor = element_blank(), 
                             panel.grid.major.y = element_blank(), 
                             axis.text.x = element_text(angle = 45, vjust = 0.5))
      )
    }
  }
  dev.off()
  
  ## Plot posterior summary time series for age-specific parameters
  pdf(paste0(plotFolder, "/PosteriorSummaries_TimeSeries.pdf"), width = 8, height = 4)
  for(x in 1:length(plotTS.params$ParamNames)){
    
    print(
      ggplot(subset(sum.data, ParamName == plotTS.params$ParamNames[x] & Year > minYear & Year <= maxYear), aes(group = Model)) + 
        geom_line(aes(x = Year, y = median, color = Model)) + 
        geom_ribbon(aes(x = Year, ymin = lCI, ymax = uCI, fill = Model), alpha = 1/nModels) + 
        scale_fill_manual(values = plot.cols) + scale_color_manual(values = plot.cols) + 
        scale_x_continuous(breaks = c(minYear:maxYear), labels = c(minYear:maxYear)) + 
        ggtitle(plotTS.params$ParamLabels[x]) +  
        theme_bw() + theme(panel.grid.minor = element_blank(), 
                           panel.grid.major.y = element_blank(), 
                           axis.text.x = element_text(angle = 45, vjust = 0.5))
    )
    
  }
  dev.off()
  
  ## Optional: return summary data
  if(returnSumData){
    return(sum.data)
  }
}
