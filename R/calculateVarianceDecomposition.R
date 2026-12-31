#' Decompose temporal variance in vital rates into covariate and random year effects
#'
#' @param post.data a list of processed posterior samples from processPosteriorSamples().
#' @param nim.data a list of input data used to fit the IPM. Used for known covariate
#' values not present in the posterior sample matrix.
#' @param Tmax integer. Number of years in the analysis.
#' @param cov.names character vector of covariate names, one per slope parameter.
#' Use "Year" for the temporal trend.
#' @param slope.names character vector of monitored slope parameter names. The
#' suffix after the last "." identifies the vital rate and its residual SD (sigma.*).
#' @param cov.labels named character vector of covariate labels (optional).
#' @param juv.only character vector of slope parameters fitted for juveniles only.
#' @param cov.offset named integer vector of offsets to covariate year indices
#' relative to the vital rate indices, named by slope parameter (default = 0).
#' @param time.offset named integer vector of offsets to the last year included
#' for each vital rate, named by vital rate (default = 0).
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param plot logical. If TRUE, saves a plot of proportional variance contributions.
#' @param save logical. If TRUE, saves the results as an .rds file and posterior
#' summaries as .csv files.
#' @param param.labels named character vector of vital rate labels (optional).
#'
#' @details For each posterior draw, temporal variation is decomposed on the
#' scale of the linear predictor (e.g. log hazard rates, log(rho - 1) for
#' conditional litter size, or logit of the underlying pregnancy component eta).
#' For earlier model fits, the litter size predictor is log(rho). Absolute
#' variance contributions are on the respective predictor scale. Intercepts and
#' additive, time-constant age effects do not contribute to temporal variance. For each
#' fitted covariate, the temporal variance of the product of the slope and
#' covariate is calculated, using posterior draws of imputed covariate values.
#' Unexplained annual variation is represented by the squared residual SD
#' (sigma.*), rather than the empirical variance of fitted random year effects.
#' Variance contributions are expressed relative to the sum of these individual
#' variances, as in Nater et al. (2021). These are not fractions of total predictor
#' variance unless the covariate effects are uncorrelated.
#'
#' The covariance diagnostic compares this sum with the temporal variance of
#' the sum of the covariate effects plus the residual variance, assuming
#' independent random year effects. The difference (Covariance) is the net
#' omitted sum of twice the pairwise covariances. Covariance_abs is the sum
#' of the absolute values of these pairwise terms, revealing cancellation.
#' Ratios of Total to Sum close to 1 indicate small net omitted covariance;
#' ratios above/below 1 indicate positive/negative net covariance.
#' Zero total individual variance makes proportions and ratios undefined (NA).
#'
#' @return a list containing posterior samples of absolute and proportional
#' variance contributions, their posterior summaries (median and credible
#' interval; n.valid gives the number of finite proportions), and sample-wise
#' covariance diagnostics with corresponding posterior summaries.
#' @export
#'
#' @examples

calculateVarianceDecomposition <- function(post.data, nim.data, Tmax,
                                            cov.names, slope.names, cov.labels = NULL,
                                            juv.only = NULL, cov.offset = NULL, time.offset = NULL,
                                            CI = 0.95, plot = TRUE, save = FALSE,
                                            param.labels = NULL){
  
  ## Check input arguments
  if(length(cov.names) != length(slope.names) || length(slope.names) == 0 ||
     anyNA(cov.names) || anyNA(slope.names) || anyDuplicated(slope.names) ||
     any(cov.names == "") || any(!grepl("\\.[^.]+$", slope.names))){
    stop("Specify matching covariate and unique slope parameter names.")
  }
  if("Random" %in% cov.names){
    stop("Random is reserved for unexplained annual variation.")
  }
  if(length(Tmax) != 1 || !is.finite(Tmax) || Tmax < 2 || Tmax != as.integer(Tmax)){
    stop("Tmax must be an integer of at least 2.")
  }
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  if(!all(juv.only %in% slope.names)){
    stop("juv.only contains slope parameters not specified in slope.names.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Identify vital rates based on slope parameter names
  param.names <- sub(".*\\.", "", slope.names)
  if(anyDuplicated(data.frame(Parameter = param.names, Covariate = cov.names))){
    stop("Specify each covariate only once per vital rate.")
  }
  
  ## Set up time and covariate offsets (0 unless specified otherwise)
  makeOffsets <- function(offset, pars){
    x <- setNames(rep(0, length(pars)), pars)
    if(length(offset) > 0){
      if(is.null(names(offset)) || anyDuplicated(names(offset)) ||
         !all(names(offset) %in% pars) || !is.numeric(offset) ||
         any(!is.finite(offset)) || any(offset != trunc(offset))){
        stop("Offsets must be named integers referring to the specified parameters.")
      }
      x[names(offset)] <- offset
    }
    return(x)
  }
  cov.offset <- makeOffsets(cov.offset, slope.names)
  time.offset <- makeOffsets(time.offset, unique(param.names))
  
  ## Set up labels and order of vital rates and covariates
  param.labels_temp <- c(mO = "Natural mortality", m0 = "Denning mortality",
                         Psi = "Pregnancy rate", rho = "Fetus number", mH = "Harvest mortality")
  if(!is.null(param.labels)){
    if(is.null(names(param.labels)) || anyDuplicated(names(param.labels)) || anyNA(param.labels)){
      stop("param.labels must be a named character vector with unique parameter names.")
    }
    param.labels_temp[names(param.labels)] <- param.labels
  }
  param.names_unique <- c(intersect(names(param.labels_temp), param.names),
                           setdiff(unique(param.names), names(param.labels_temp)))
  param.labels <- setNames(param.names_unique, param.names_unique)
  param.labels[intersect(names(param.labels_temp), param.names_unique)] <-
    param.labels_temp[intersect(names(param.labels_temp), param.names_unique)]
  
  cov.names_unique <- c(setdiff(unique(cov.names), "Year"), intersect("Year", cov.names), "Random")
  cov.labels_temp <- setNames(cov.names_unique, cov.names_unique)
  if("Year" %in% cov.names){cov.labels_temp["Year"] <- "Time trend"}
  cov.labels_temp["Random"] <- "Random year effects"
  if(!is.null(cov.labels)){
    if(is.null(names(cov.labels)) || anyDuplicated(names(cov.labels)) || anyNA(cov.labels)){
      stop("cov.labels must be a named character vector with unique covariate names.")
    }
    cov.labels_temp[intersect(names(cov.labels), cov.names_unique)] <-
      cov.labels[intersect(names(cov.labels), cov.names_unique)]
  }
  
  ## Extract posterior samples
  out.mat <- post.data$sampleMat
  if(!is.matrix(out.mat) || !is.numeric(out.mat) || nrow(out.mat) < 1 ||
     is.null(colnames(out.mat)) || anyDuplicated(colnames(out.mat))){
    stop("post.data$sampleMat must be a numeric posterior sample matrix with unique column names.")
  }
  nosamples <- nrow(out.mat)
  sigma.names <- paste0("sigma.", param.names_unique)
  if(!all(c(slope.names, sigma.names) %in% colnames(out.mat))){
    stop("Missing slope or residual SD parameters in post.data$sampleMat.")
  }
  if(any(!is.finite(out.mat[, c(slope.names, sigma.names), drop = FALSE])) ||
     any(out.mat[, sigma.names, drop = FALSE] < 0)){
    stop("Slope parameters and residual SDs must be finite, and SDs non-negative.")
  }
  
  #----------------------------------#
  # Calculate variance contributions #
  #----------------------------------#
  
  ## Extract covariate samples for the relevant years
  getCovSamples <- function(cov.name, t){
    if(cov.name == "Year"){
      return(matrix(rep(t, each = nosamples), nrow = nosamples))
    }
    
    # Use monitored covariate values whenever available
    cov.samples <- matrix(NA_real_, nrow = nosamples, ncol = length(t))
    idx <- match(paste0(cov.name, "[", t, "]"), colnames(out.mat))
    if(any(!is.na(idx))){
      cov.samples[, !is.na(idx)] <- out.mat[, idx[!is.na(idx)], drop = FALSE]
    }
    
    # For unmonitored years, only use known values from the fitted input data
    if(any(is.na(idx))){
      x <- nim.data[[cov.name]]
      if(!is.numeric(x) || length(x) < max(t[is.na(idx)]) ||
         any(!is.finite(x[t[is.na(idx)]]))){
        stop(paste0("Missing covariate samples for ", cov.name,
                    ". Monitor imputed covariate values when fitting the IPM."))
      }
      cov.samples[, is.na(idx)] <- matrix(rep(x[t[is.na(idx)]], each = nosamples),
                                           nrow = nosamples)
    }
    if(any(!is.finite(cov.samples))){
      stop(paste0("Non-finite covariate samples for ", cov.name, "."))
    }
    return(cov.samples)
  }
  
  ## Summarize a posterior quantity (NA if no finite samples)
  getQuantiles <- function(x){
    x <- x[is.finite(x)]
    if(length(x) == 0){return(rep(NA_real_, 3))}
    return(quantile(x, probs = probs, names = FALSE))
  }
  
  ## Set up lists to store results for each vital rate
  results <- results.sum <- diagnostics <- diagnostics.sum <- list()
  
  for(p in param.names_unique){
    
    # Identify fitted slopes and time indices
    idx <- which(param.names == p)
    t.end <- Tmax + time.offset[p]
    if(t.end < 2 || t.end > Tmax){
      stop(paste0("Invalid time indices for ", p, "."))
    }
    t <- 1:t.end
    
    # Calculate separate decompositions if juvenile-specific slopes are fitted
    ages <- if(any(slope.names[idx] %in% juv.only)){c("Juvenile", "Adult")}else{"All"}
    
    # Calculate centred covariate effects and their temporal variances
    effects <- var.comp <- list()
    for(j in idx){
      cov.name <- cov.names[j]
      slope.name <- slope.names[j]
      t.cov <- t + cov.offset[slope.name]
      if(any(t.cov < 1 | t.cov > Tmax)){
        stop(paste0("Covariate indices outside 1:Tmax for ", slope.name, "."))
      }
      cov.samples <- getCovSamples(cov.name, t.cov)
      eff <- cov.samples*out.mat[, slope.name]
      eff <- eff - rowMeans(eff)
      effects[[cov.name]] <- eff
      var.comp[[cov.name]] <- rowSums(eff^2)/(length(t)-1)
    }
    
    # Calculate unexplained annual variance
    var.comp$Random <- out.mat[, paste0("sigma.", p)]^2
    
    for(a in ages){
      param.label <- unname(param.labels[p])
      if(a != "All"){param.label <- paste(a, tolower(param.label))}
      if(param.label %in% names(results)){
        stop("Vital rate/age labels must be unique.")
      }
      
      # Exclude juvenile-specific slopes from the adult decomposition
      idx_a <- idx
      if(a == "Adult"){idx_a <- idx[!(slope.names[idx] %in% juv.only)]}
      cov_a <- cov.names[idx_a]
      V <- do.call("cbind", var.comp[c(cov_a, "Random")])
      colnames(V) <- c(cov_a, "Random")
      Vsum <- rowSums(V)
      
      # Calculate proportional contributions as in the original analysis
      props_a <- V/Vsum
      props_a[Vsum == 0, ] <- NA_real_
      
      # Calculate omitted covariance terms and total predictor variance
      Vcov <- Vcov_abs <- rep(0, nosamples)
      if(length(cov_a) > 1){
        for(i in 1:(length(cov_a)-1)){
          for(j in (i+1):length(cov_a)){
            C <- 2*rowSums(effects[[cov_a[i]]]*effects[[cov_a[j]]])/(length(t)-1)
            Vcov <- Vcov + C
            Vcov_abs <- Vcov_abs + abs(C)
          }
        }
      }
      Vtotal <- var.comp$Random
      if(length(cov_a) > 0){
        Vtotal <- Vtotal + rowSums(Reduce("+", effects[cov_a])^2)/(length(t)-1)
      }
      if(any(!is.finite(Vsum)) || any(!is.finite(Vtotal)) || any(!is.finite(Vcov_abs))){
        stop(paste0("Non-finite variance contributions for ", param.label, "."))
      }
      if(!isTRUE(all.equal(Vsum + Vcov, Vtotal, check.attributes = FALSE))){
        stop(paste0("Variance and covariance contributions do not sum to total variance for ", param.label, "."))
      }
      
      # Collate posterior samples and summaries of contributions
      results[[param.label]] <- data.frame(SampleID = rep(1:nosamples, ncol(V)),
                                            Parameter = param.label,
                                            Covariate = rep(colnames(V), each = nosamples),
                                            Variance = as.vector(V),
                                            Proportion = as.vector(props_a))
      results.sum[[param.label]] <- do.call("rbind", lapply(1:ncol(V), function(j){
        q.V <- getQuantiles(V[, j])
        q.p <- getQuantiles(props_a[, j])
        data.frame(Parameter = param.label, Covariate = colnames(V)[j],
                   Variance_lCI = q.V[1], Variance_median = q.V[2], Variance_uCI = q.V[3],
                   lCI = q.p[1], median = q.p[2], uCI = q.p[3],
                   n.valid = sum(is.finite(props_a[, j])))
      }))
      
      # Collate covariance diagnostics and posterior summaries
      ratio <- Vtotal/Vsum
      ratio[Vsum == 0] <- NA_real_
      check <- data.frame(Sum = Vsum, Total = Vtotal, Covariance = Vcov,
                           Covariance_abs = Vcov_abs, Total_vs_Sum = ratio)
      diagnostics[[param.label]] <- data.frame(SampleID = 1:nosamples,
                                               Parameter = param.label, check)
      diagnostics.sum[[param.label]] <- do.call("rbind", lapply(names(check), function(x){
        q <- getQuantiles(check[[x]])
        data.frame(Parameter = param.label, Quantity = x,
                   lCI = q[1], median = q[2], uCI = q[3],
                   n.valid = sum(is.finite(check[[x]])))
      }))
    }
  }
  
  ## Collate results and remove redundant row names
  results <- do.call("rbind", results)
  results.sum <- do.call("rbind", results.sum)
  diagnostics <- do.call("rbind", diagnostics)
  diagnostics.sum <- do.call("rbind", diagnostics.sum)
  rownames(results) <- rownames(results.sum) <- NULL
  rownames(diagnostics) <- rownames(diagnostics.sum) <- NULL
  
  #------------------#
  # Visualize results #
  #------------------#
  
  if(plot){
    if(!dir.exists("Plots")){dir.create("Plots")}
    plot.data <- results[is.finite(results$Proportion), ]
    if(nrow(plot.data) > 0){
      plot.data$Parameter <- factor(plot.data$Parameter, levels = unique(results$Parameter))
      plot.data$Covariate <- factor(plot.data$Covariate, levels = cov.names_unique)
      
      p <- ggplot2::ggplot(plot.data, ggplot2::aes(x = Covariate, y = Proportion)) +
        see::geom_violinhalf(ggplot2::aes(fill = Covariate), color = NA, scale = "width", trim = TRUE) +
        ggplot2::scale_fill_viridis_d(labels = cov.labels_temp, drop = FALSE) +
        ggplot2::facet_wrap(~Parameter, ncol = 3, drop = FALSE) +
        ggplot2::xlab("") + ggplot2::ylab("Relative contribution to temporal variance") +
        ggplot2::coord_flip(ylim = c(0, 1)) +
        ggplot2::theme_bw() +
        ggplot2::theme(panel.grid = ggplot2::element_blank(), axis.text.y = ggplot2::element_blank(),
                      axis.ticks.y = ggplot2::element_blank(), legend.position = "bottom",
                      legend.title = ggplot2::element_blank()) +
        ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2))
      
      ggplot2::ggsave("Plots/VarianceDecomposition_Violins.pdf", plot = p,
                      width = 10, height = 2.5*ceiling(length(unique(results$Parameter))/3) + 1)
    }else{
      warning("No finite proportional variance contributions available for plotting.")
    }
  }
  
  ## Assemble and return results
  varDecomp <- list(samples = results, summary = results.sum,
                     diagnostics = list(samples = diagnostics, summary = diagnostics.sum))
  if(save){
    saveRDS(varDecomp, "VarianceDecomposition.rds")
    write.csv(results.sum, "VarianceDecomposition_summary.csv", row.names = FALSE)
    write.csv(diagnostics.sum, "VarianceDecomposition_diagnostics.csv", row.names = FALSE)
  }
  return(varDecomp)
}
