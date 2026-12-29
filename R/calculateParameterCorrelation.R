#' Calculate posterior summaries of temporal parameter correlations
#'
#' @param post.data a list of processed posterior samples from processPosteriorSamples().
#' @param Amax integer. Number of age classes.
#' @param Tmax integer. Number of years in the analysis.
#' @param RepAgeClass integer. Representative reproductive age in years
#' (range 1 to Amax-1, default = 2). The first-breeding comparison with juvenile
#' survival always uses age class index 2.
#' @param CI numeric. Width of the outer credible interval (default = 0.95).
#' Must be larger than 0.5; the inner credible interval is always 50%.
#' @param plot logical. If TRUE, saves correlation heatmaps and posterior density plots.
#' @param save logical. If TRUE (default), saves both summary tables as .csv
#' files and the list of tables as an .rds file.
#'
#' @details Pearson correlations across matched years are calculated separately
#' for each posterior sample. Population size is represented by the total
#' population (N.tot), the population excluding immigrants (N.local), the
#' population excluding juveniles (N.ad), or local recruits (R.tot).
#' The first year is excluded for comparisons involving Imm or N.local because
#' immigration is not estimated in that year. Harvest and adult natural mortality
#' are represented by age class index 2. Harvest mortality differs among age
#' classes only by a multiplicative constant and thus yields identical temporal
#' correlations. Reproductive rates use the specified reproductive age, except
#' for pregnancy rate versus preceding juvenile survival (age index 2).
#' Immigration is correlated with survival and mortality at the same model
#' index to assess potential compensation during the ongoing annual interval.
#' Correlations with preceding survival are used for compensatory reproduction.
#'
#' Correlations of estimated temporal series reflect a mixture of process and
#' sampling correlation, shared environmental drivers, and structural
#' dependencies in the IPM. For example, population size appears in the
#' denominator of lambda, and local recruitment and immigration are constrained
#' by their sum in juvenile population size. Correlations are not direct
#' estimates of density dependence or individual-level life history trade-offs.
#' Non-finite or constant paired time series yield undefined correlations (NA);
#' the number of affected posterior samples is reported in a warning.
#'
#' @return a list of two dataframes (density and compensation) with the
#' parameter combination, number of paired years, posterior median, outer and
#' 50% credible intervals, and Evidence (** outer interval excludes zero,
#' * 50% interval excludes zero, - otherwise; NA if undefined).
#' @export
#'
#' @examples

calculate_ParameterCorrelation <- function(post.data, Amax, Tmax,
                                           RepAgeClass = 2, CI = 0.95,
                                           plot = TRUE, save = TRUE){
  
  ## Check input arguments
  if(length(Amax) != 1 || !is.finite(Amax) || Amax < 2 || Amax != trunc(Amax)){
    stop("Amax must be an integer of at least 2.")
  }
  if(length(Tmax) != 1 || !is.finite(Tmax) || Tmax < 5 || Tmax != trunc(Tmax)){
    stop("Tmax must be an integer of at least 5 (at least 3 paired years per correlation).")
  }
  if(length(RepAgeClass) != 1 || !(RepAgeClass %in% 1:(Amax-1))){
    stop("RepAgeClass must be specified as years of age (range 1 to Amax-1).")
  }
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0.5 || CI >= 1){
    stop("CI must be between 0.5 and 1.")
  }
  if(!is.logical(plot) || length(plot) != 1 || is.na(plot) ||
     !is.logical(save) || length(save) != 1 || is.na(save)){
    stop("plot and save must be TRUE or FALSE.")
  }
  probs <- c(0.5, (1-CI)/2, 0.25, 0.75, 1-(1-CI)/2)
  CI.label <- paste0(format(100*CI, trim = TRUE), "% CI width")
  
  ## Extract posterior samples
  out.mat <- post.data$sampleMat
  if(!is.matrix(out.mat) || !is.numeric(out.mat) || nrow(out.mat) < 1 ||
     is.null(colnames(out.mat)) || anyDuplicated(colnames(out.mat))){
    stop("post.data$sampleMat must be a numeric posterior sample matrix with unique column names.")
  }
  nosamples <- nrow(out.mat)
  t <- 1:Tmax
  t.mort <- 1:(Tmax-1)
  a.rep <- RepAgeClass + 1
  
  getSamples <- function(param, yrs = t, a = NULL){
    if(is.null(a)){
      par.names <- paste0(param, "[", yrs, "]")
    }else{
      par.names <- paste0(param, "[", a, ", ", yrs, "]")
    }
    if(!all(par.names %in% colnames(out.mat))){
      stop(paste0("Missing posterior samples: ", paste(setdiff(par.names, colnames(out.mat)), collapse = ", ")))
    }
    return(out.mat[, par.names, drop = FALSE])
  }
  
  #--------------------------------#
  # Assemble parameter time series #
  #--------------------------------#
  
  ## Extract population sizes and immigration
  Ntot <- getSamples("N.tot")
  Nad <- Ntot - getSamples("N", a = 1)
  Rtot <- getSamples("R.tot")
  Imm <- cbind(NA_real_, getSamples("Imm", yrs = 2:Tmax))
  Nloc <- Nad + Rtot
  Nloc[, 1] <- NA_real_
  
  ## Check identity for local population size (excluding the initial year)
  Nloc_check <- Ntot[, 2:Tmax, drop = FALSE] - Imm[, 2:Tmax, drop = FALSE]
  Nloc_temp <- Nloc[, 2:Tmax, drop = FALSE]
  if(any(is.finite(Nloc_check) & is.finite(Nloc_temp) & abs(Nloc_check-Nloc_temp) > 1e-8)){
    stop("Local population size does not agree with N.tot - Imm. Check posterior samples.")
  }
  
  ## Extract mortality and survival (interval t to t+1)
  mH <- getSamples("mH", yrs = t.mort, a = 2)
  mOj <- getSamples("mO", yrs = t.mort, a = 1)
  mOa <- getSamples("mO", yrs = t.mort, a = 2)
  Sj <- getSamples("S", yrs = t.mort, a = 1)
  Sa <- getSamples("S", yrs = t.mort, a = 2)
  
  ## Extract reproductive parameters and realized population growth
  Psi <- getSamples("Psi", a = a.rep)
  Psi1 <- getSamples("Psi", a = 2)
  rho <- getSamples("rho", a = a.rep)
  m0 <- getSamples("m0t")
  lambda <- getSamples("lambda", yrs = t.mort)
  
  ## Arrange all time series on the common set of year indices
  psi.name <- paste0("Psi[", a.rep, ",t]")
  rho.name <- paste0("rho[", a.rep, ",t]")
  par.data <- list("N.tot[t]" = Ntot,
                   "N.local[t]" = Nloc,
                   "N.ad[t]" = Nad,
                   "N.tot[t-1]" = cbind(NA_real_, Ntot[, t.mort, drop = FALSE]),
                   "R.tot[t]" = Rtot,
                   "Imm[t]" = Imm,
                   "lambda[t]" = cbind(lambda, NA_real_),
                   "mH[t]" = cbind(mH, NA_real_),
                   "mO[juv,t]" = cbind(mOj, NA_real_),
                   "mO[ad,t]" = cbind(mOa, NA_real_),
                   "S[juv,t]" = cbind(Sj, NA_real_),
                   "S[ad,t]" = cbind(Sa, NA_real_),
                   "S[juv,t-1]" = cbind(NA_real_, Sj),
                   "S[ad,t-1]" = cbind(NA_real_, Sa),
                   "Psi[2,t]" = Psi1,
                   "m0[t]" = m0)
  par.data[[psi.name]] <- Psi
  par.data[[rho.name]] <- rho
  
  #--------------------------------#
  # Specify parameter combinations #
  #--------------------------------#
  
  ## Density dependence
  corr.density <- data.frame(Parameter = c(rep("lambda[t]", 2), rep("Imm[t]", 2),
                                           rep("mH[t]", 2), rep("mO[juv,t]", 2), rep("mO[ad,t]", 2),
                                           rep(psi.name, 2), rep(rho.name, 2), "m0[t]"),
                             Covariate = c("N.tot[t]", "N.local[t]", "N.local[t]", "R.tot[t]",
                                           rep(c("N.tot[t]", "N.local[t]"), 3),
                                           rep(c("N.ad[t]", "N.tot[t-1]"), 2), "N.ad[t]"),
                             First = c(1, 2, 2, 2, rep(c(1, 2), 5), 1),
                             Last = c(rep(Tmax-1, 2), rep(Tmax, 2), rep(Tmax-1, 6), rep(Tmax, 5)),
                             stringsAsFactors = FALSE)
  
  ## Vital rate compensation
  corr.comp <- data.frame(Parameter = c(rep("mH[t]", 2), "Psi[2,t]", psi.name, rep("Imm[t]", 5)),
                          Covariate = c("mO[juv,t]", "mO[ad,t]", "S[juv,t-1]", "S[ad,t-1]",
                                        "S[juv,t]", "S[ad,t]", "mH[t]", "mO[juv,t]", "mO[ad,t]"),
                          First = c(1, 1, rep(2, 7)),
                          Last = c(Tmax-1, Tmax-1, Tmax, Tmax, rep(Tmax-1, 5)),
                          stringsAsFactors = FALSE)
  
  #-------------------------------------#
  # Calculate and summarize correlations #
  #-------------------------------------#
  
  ## Calculate sample-wise Pearson correlations across matched years
  calcCor <- function(x, y){
    r <- rep(NA_real_, nrow(x))
    ok <- which(rowSums(!is.finite(x)) == 0 & rowSums(!is.finite(y)) == 0)
    if(length(ok) > 0){
      x <- x[ok, , drop = FALSE]
      y <- y[ok, , drop = FALSE]
      # Constant time series have undefined correlations
      nonconst <- which(rowSums(x != x[, 1]) > 0 & rowSums(y != y[, 1]) > 0)
      if(length(nonconst) > 0){
        x <- x[nonconst, , drop = FALSE]
        y <- y[nonconst, , drop = FALSE]
        x <- x - rowMeans(x)
        y <- y - rowMeans(y)
        r_temp <- rowSums(x*y)/(sqrt(rowSums(x^2))*sqrt(rowSums(y^2)))
        r_temp[!is.finite(r_temp)] <- NA_real_
        r[ok[nonconst]] <- pmax(-1, pmin(1, r_temp))
      }
    }
    return(r)
  }
  
  ## Calculate correlations for each of the specified pairs
  calcCorData <- function(pairs){
    corr.mat <- matrix(NA_real_, nrow = nosamples, ncol = nrow(pairs))
    for(p in 1:nrow(pairs)){
      yrs <- pairs$First[p]:pairs$Last[p]
      x <- par.data[[pairs$Parameter[p]]][, yrs, drop = FALSE]
      y <- par.data[[pairs$Covariate[p]]][, yrs, drop = FALSE]
      corr.mat[, p] <- calcCor(x, y)
    }
    colnames(corr.mat) <- paste(pairs$Parameter, pairs$Covariate, sep = " ~ ")
    
    # Report undefined coefficients without silently changing the set of years
    n.invalid <- colSums(!is.finite(corr.mat))
    if(any(n.invalid > 0)){
      warning(paste0("Undefined correlations (number of posterior samples): ",
                     paste(paste0(names(n.invalid)[n.invalid > 0], ": ", n.invalid[n.invalid > 0]),
                           collapse = "; ")), call. = FALSE)
    }
    return(corr.mat)
  }
  
  ## Summarize posterior distributions using the red fox table convention
  summarizeCor <- function(corr.mat, pairs){
    q <- t(vapply(1:ncol(corr.mat), function(p){
      x <- corr.mat[, p]
      if(!any(is.finite(x))){return(rep(NA_real_, length(probs)))}
      return(quantile(x[is.finite(x)], probs = probs, names = FALSE))
    }, numeric(length(probs))))
    colnames(q) <- names(quantile(0, probs = probs))
    Evidence <- ifelse(q[, 2] > 0 | q[, 5] < 0, "**",
                       ifelse(q[, 3] > 0 | q[, 4] < 0, "*", "-"))
    results <- data.frame(Parameter = colnames(corr.mat),
                          N_years = pairs$Last - pairs$First + 1,
                          q, Evidence = Evidence, check.names = FALSE)
    rownames(results) <- NULL
    return(results)
  }
  
  corr.density_mat <- calcCorData(corr.density)
  corr.comp_mat <- calcCorData(corr.comp)
  density.sum <- summarizeCor(corr.density_mat, corr.density)
  comp.sum <- summarizeCor(corr.comp_mat, corr.comp)
  
  #------------------#
  # Visualize results #
  #------------------#
  
  if(plot){
    if(!dir.exists("Plots")){dir.create("Plots")}
    
    ## Make heatmaps and density diagrams for the specified correlations
    plotCor <- function(corr.mat, pairs, results, cov.order, file.suffix){
      
      # Set up panel positions and posterior summaries
      par.order <- unique(pairs$Parameter)
      plot.data <- data.frame(Parameter = factor(pairs$Parameter, levels = par.order),
                              Covariate = factor(pairs$Covariate, levels = cov.order),
                              median = results[[3]],
                              CIwidth = results[[7]] - results[[4]],
                              stringsAsFactors = FALSE)
      plot.data$zero <- 0
      plot.data$Label <- ifelse(is.finite(plot.data$median), sprintf("%.2f", plot.data$median), "NA")
      plot.data$TextColour <- ifelse(abs(plot.data$median) > 0.7, "white", "black")
      plot.data$TextColour[is.na(plot.data$TextColour)] <- "black"
      plot.data$CIlabel <- ifelse(is.finite(plot.data$CIwidth), sprintf("%.2f", plot.data$CIwidth), "NA")
      plot.data$CITextColour <- ifelse(is.finite(plot.data$CIwidth) & plot.data$CIwidth > 1, "white", "black")
      
      # Heatmap of posterior medians
      p_med <- ggplot2::ggplot(plot.data, ggplot2::aes(x = Covariate, y = Parameter, fill = median)) +
        ggplot2::geom_tile(color = "grey85") +
        ggplot2::geom_text(ggplot2::aes(label = Label, color = TextColour), size = 3.2) +
        ggplot2::scale_color_identity() +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                                      midpoint = 0, limits = c(-1, 1), na.value = "grey85",
                                      name = "Posterior\nmedian") +
        ggplot2::scale_x_discrete(drop = FALSE, position = "top") +
        ggplot2::scale_y_discrete(limits = rev(par.order), drop = FALSE) +
        ggplot2::coord_fixed() +
        ggplot2::labs(title = "(a) Posterior median", x = NULL, y = NULL) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 35, hjust = 0),
                       plot.title.position = "plot", plot.title = ggplot2::element_text(hjust = 0))
      
      # Heatmap of credible interval widths
      p_CI <- ggplot2::ggplot(plot.data, ggplot2::aes(x = Covariate, y = Parameter, fill = CIwidth)) +
        ggplot2::geom_tile(color = "grey85") +
        ggplot2::geom_text(ggplot2::aes(label = CIlabel, color = CITextColour), size = 3.2) +
        ggplot2::scale_color_identity() +
        ggplot2::scale_fill_gradient(low = "white", high = "black", limits = c(0, 2),
                                     na.value = "grey85", name = CI.label) +
        ggplot2::scale_x_discrete(drop = FALSE, position = "top") +
        ggplot2::scale_y_discrete(limits = rev(par.order), drop = FALSE) +
        ggplot2::coord_fixed() +
        ggplot2::labs(title = "(b) Uncertainty", x = NULL, y = NULL) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                       axis.ticks = ggplot2::element_blank(), axis.text.x = ggplot2::element_text(angle = 35, hjust = 0),
                       plot.title.position = "plot", plot.title = ggplot2::element_text(hjust = 0))
      
      ggplot2::ggsave(paste0("Plots/ParamCorr_", file.suffix, "_Heatmap.pdf"),
                      plot = patchwork::wrap_plots(p_med, p_CI, ncol = 1),
                      width = max(7, 0.8*length(cov.order)+3),
                      height = 2*(0.55*length(par.order)+1.5))
      
      # Make posterior density data for analyzed cells only. Scale each density
      # to its own maximum so shapes are comparable without a common y-axis.
      dens.data <- list()
      point.data <- plot.data[FALSE, ]
      for(p in 1:nrow(pairs)){
        x <- corr.mat[, p]
        x <- x[is.finite(x)]
        if(length(x) > 1 && any(x != x[1])){
          # Reflect the density at the bounds of the correlation coefficient
          dens <- density(c(x, -2-x, 2-x), bw = bw.nrd0(x), from = -1, to = 1, n = 512)
          dens.data[[length(dens.data)+1]] <- data.frame(Parameter = plot.data$Parameter[p],
                                                         Covariate = plot.data$Covariate[p],
                                                         Correlation = dens$x,
                                                         Density = dens$y/max(dens$y))
        }else if(length(x) > 0){
          point.data <- rbind(point.data, plot.data[p, ])
        }
      }
      dens.data <- do.call("rbind", dens.data)
      
      # Density diagram (empty panels correspond to untested combinations)
      p_dens <- ggplot2::ggplot(plot.data) +
        ggplot2::geom_rect(xmin = -1, xmax = 1, ymin = 0, ymax = 1.04,
                           fill = "white", color = "grey75", linewidth = 0.3)
      if(!is.null(dens.data)){
        p_dens <- p_dens +
          ggplot2::geom_area(data = dens.data, ggplot2::aes(x = Correlation, y = Density),
                             fill = "#2166AC", alpha = 0.6)
      }
      p_dens <- p_dens +
        ggplot2::geom_vline(data = plot.data, ggplot2::aes(xintercept = zero),
                            linetype = "dashed", color = "grey45", linewidth = 0.4) +
        ggplot2::geom_vline(data = plot.data[is.finite(plot.data$median), ],
                            ggplot2::aes(xintercept = median), color = "#B2182B", linewidth = 0.5)
      if(nrow(point.data) > 0){
        p_dens <- p_dens + ggplot2::geom_text(data = point.data, x = 0, y = 0.88,
                                              label = "Point mass", size = 2.5)
      }
      if(any(!is.finite(plot.data$median))){
        p_dens <- p_dens + ggplot2::geom_text(data = plot.data[!is.finite(plot.data$median), ],
                                              x = 0, y = 0.5, label = "NA", size = 3)
      }
      p_dens <- p_dens +
        ggplot2::facet_grid(Parameter ~ Covariate, switch = "y", drop = FALSE) +
        ggplot2::scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1),
                                    expand = ggplot2::expansion(mult = 0)) +
        ggplot2::scale_y_continuous(limits = c(0, 1.04), expand = ggplot2::expansion(mult = 0)) +
        ggplot2::labs(x = "Correlation coefficient", y = NULL) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_blank(),
                       strip.background = ggplot2::element_blank(), strip.placement = "outside",
                       strip.text.y.left = ggplot2::element_text(angle = 0),
                       axis.ticks.y = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
                       axis.text.x = ggplot2::element_text(size = 8),
                       panel.spacing = grid::unit(0.3, "lines"))
      
      ggplot2::ggsave(paste0("Plots/ParamCorr_", file.suffix, "_Densities.pdf"), plot = p_dens,
                      width = max(8, 1.15*length(cov.order)+2),
                      height = max(4, 0.85*length(par.order)+1.5))
    }
    
    ## Plot density dependence and vital rate compensation
    plotCor(corr.density_mat, corr.density, density.sum,
            cov.order = c("N.tot[t]", "N.local[t]", "N.ad[t]", "N.tot[t-1]", "R.tot[t]"),
            file.suffix = "DensityDependence")
    plotCor(corr.comp_mat, corr.comp, comp.sum,
            cov.order = c("mO[juv,t]", "mO[ad,t]", "S[juv,t-1]", "S[ad,t-1]",
                          "S[juv,t]", "S[ad,t]", "mH[t]"),
            file.suffix = "Compensation")
  }
  
  ## Assemble, save (optional), and return posterior summaries
  paramCorr <- list(density = density.sum, compensation = comp.sum)
  if(save){
    saveRDS(paramCorr, "ParameterCorrelations.rds")
    write.csv(density.sum, "ParameterCorrelations_density.csv", row.names = FALSE)
    write.csv(comp.sum, "ParameterCorrelations_VRcompensation.csv", row.names = FALSE)
  }
  return(paramCorr)
}
