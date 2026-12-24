#' Check approximation quality of a fixed design transient LTRE
#'
#' @param LTRE_results a list of results from runLTRE_fixedDesign_allYears().
#' @param paramSamples a list of posterior samples from extractParamSamples().
#' @param Amax integer. Number of age classes.
#' @param Tmax integer. Number of years in the analysis.
#' @param minYear integer. First year in the analysis.
#' @param CI numeric. Width of the credible interval (default = 0.95).
#' @param plot logical. If TRUE, saves diagnostic scatterplots in the "Plots" folder.
#' @param save logical. If TRUE, saves posterior summaries as .csv files.
#'
#' @details For each pair of growth intervals, compare the realized change in
#' lambda, the deterministic projected change, and the sum of LTRE contributions.
#' The absolute immigration projection represents the IPM's demographic
#' expectation. For perRecruit, the recruitment-based projection differs from
#' this expectation and its additional discrepancy is evaluated separately.
#'
#' Errors are calculated within posterior draws before summarizing. Total error
#' (LTRE minus realized change) is separated into projection discrepancy
#' (projected minus realized), parameterization discrepancy (perRecruit only),
#' and Taylor approximation error (LTRE minus the selected projection).
#' Bias is the median signed error, AbsError the median absolute error, and
#' RMSE the root mean squared error across draws. Values near zero indicate
#' agreement; large projection discrepancies may reflect demographic stochasticity
#' rather than an inaccurate LTRE. Error credible intervals quantify uncertainty
#' in each signed difference. Years label the junction of adjacent growth
#' intervals (the later interval's starting census), as in the fixed LTRE plots.
#'
#' @return a list with year-specific medians of changes in lambda and total
#' error diagnostics, separate bias and RMSE for the sources of discrepancy,
#' and posterior summaries (medians and credible intervals) of changes and
#' signed errors. The scatterplots compare year-specific medians, not summed
#' marginal medians of individual contributions.
#' @export
#'
#' @examples

checkLTRE_fixedDesign <- function(LTRE_results, paramSamples, Amax, Tmax, minYear,
                                   CI = 0.95, plot = FALSE, save = FALSE){
  
  if(length(CI) != 1 || !is.finite(CI) || CI <= 0 || CI >= 1){
    stop("CI must be between 0 and 1.")
  }
  probs <- c((1-CI)/2, 0.5, 1-(1-CI)/2)
  
  ## Extract immigration parameterization and posterior samples
  Immigration <- LTRE_results$Immigration
  if(length(Immigration) != 1 || !(Immigration %in% c("perCapita", "absolute", "perRecruit"))){
    stop("LTRE results lack valid immigration parameterization information.")
  }
  p <- paramSamples$t
  nosamples <- nrow(p$lambda)
  if(!is.matrix(p$lambda) || Amax < 2 || Tmax < 3 || ncol(p$lambda) != Tmax-1 ||
     !identical(dim(p$n), c(as.integer(nosamples), as.integer(Amax), as.integer(Tmax)))){
    stop("Posterior sample dimensions do not match Amax and Tmax.")
  }
  if(!identical(dim(p$N_tot), c(as.integer(nosamples), as.integer(Tmax))) ||
     any(!is.finite(p$N_tot[, 1:(Tmax-1)])) || any(p$N_tot[, 1:(Tmax-1)] <= 0)){
    stop("Total population sizes must be finite and positive at the start of each growth interval.")
  }
  
  ## Calculate projected growth for each posterior sample and growth interval
  lambda_Imm <- lambda_LTRE <- matrix(NA, nrow = nosamples, ncol = Tmax-1)
  a.next <- pmin(2:(Amax+1), Amax)
  
  for(t in 1:(Tmax-1)){
    S <- matrix(p$S[, , t], nrow = nosamples, ncol = Amax)
    n <- matrix(p$n[, , t], nrow = nosamples, ncol = Amax)
    F <- 0.5*matrix(p$Psi[, a.next, t+1], nrow = nosamples, ncol = Amax)*
      matrix(p$rho[, a.next, t+1], nrow = nosamples, ncol = Amax)*p$S0[, t+1]
    
    surv <- rowSums(S*n)
    recr <- rowSums(S*n*F)
    
    lambda_Imm[, t] <- surv + recr + p$Imm[, t+1]/p$N_tot[, t]
    lambda_LTRE[, t] <- switch(Immigration,
                                absolute = lambda_Imm[, t],
                                perCapita = surv + recr + p$immPC[, t+1],
                                perRecruit = surv + recr*(1 + p$immPR[, t+1]))
  }
  
  if(any(!is.finite(p$lambda)) || any(!is.finite(lambda_Imm)) || any(!is.finite(lambda_LTRE))){
    stop("Non-finite realized or projected population growth. Check posterior samples.")
  }
  if(Immigration == "perCapita" &&
     !isTRUE(all.equal(lambda_Imm, lambda_LTRE, check.attributes = FALSE))){
    stop("Absolute and per-capita immigration projections do not agree.")
  }
  
  ## Identify the pairs of growth intervals in the LTRE results
  t_pairs <- unique(LTRE_results$contData_summary[, c("t1", "t2")])
  t_pairs <- t_pairs[order(t_pairs$t1, t_pairs$t2), ]
  pair.names <- paste0("t", t_pairs$t1, "t", t_pairs$t2)
  if(nrow(t_pairs) != Tmax-2 || !all(t_pairs$t1 == 1:(Tmax-2)) ||
     !all(t_pairs$t2 == t_pairs$t1 + 1) ||
     !setequal(pair.names, names(LTRE_results$contList$other)) ||
     !setequal(pair.names, names(LTRE_results$contList$cont))){
    stop("Fixed LTRE results do not contain the expected adjacent growth intervals.")
  }
  
  ## Compare changes in population growth and decompose approximation errors
  fixed.check <- error.check <- change.summary <- error.summary <- data.frame()
  
  summarize <- function(x, Year){
    quantiles <- t(apply(x, 2, quantile, probs = probs))
    colnames(quantiles) <- c("lCI", "median", "uCI")
    results <- cbind(data.frame(Year = Year, Quantity = colnames(x)), quantiles)
    rownames(results) <- NULL
    return(results)
  }
  
  for(t in 1:nrow(t_pairs)){
    t_pair <- c(t_pairs$t1[t], t_pairs$t2[t])
    Year <- minYear + t_pair[2] - 1
    x <- LTRE_results$contList$other[[pair.names[t]]]
    realized <- p$lambda[, t_pair[2]] - p$lambda[, t_pair[1]]
    projected <- lambda_Imm[, t_pair[2]] - lambda_Imm[, t_pair[1]]
    projected.LTRE <- lambda_LTRE[, t_pair[2]] - lambda_LTRE[, t_pair[1]]
    explained <- x$total.contSum
    
    ## Check correspondence between LTRE results and parameter samples
    if(!isTRUE(all.equal(realized, x$delta_lambda, check.attributes = FALSE)) ||
       length(explained) != nosamples || any(!is.finite(explained))){
      stop(paste("Fixed LTRE results do not match posterior samples for", Year))
    }
    
    # Check sum of contributions (exclude duplicate age-group summaries)
    cont <- LTRE_results$contList$cont[[pair.names[t]]]
    cont <- cont[!grepl("_(sum|adult)$", names(cont))]
    if(!length(cont) || anyDuplicated(names(cont)) || any(lengths(cont) != nosamples) ||
       !isTRUE(all.equal(Reduce("+", cont), explained, check.attributes = FALSE))){
      stop(paste("Individual LTRE contributions do not sum to total.contSum for", Year))
    }
    
    ## Calculate errors within posterior samples
    error <- explained - realized
    error.proj <- projected - realized
    error.LTRE <- explained - projected.LTRE
    
    changes <- data.frame(Realized = realized, Projected = projected)
    errors <- data.frame(Projection = error.proj)
    if(Immigration == "perRecruit"){
      changes$Projected_LTRE <- projected.LTRE
      errors$Parameterization <- projected.LTRE - projected
    }
    changes$Explained <- explained
    errors$LTRE <- error.LTRE
    errors$Total <- error
    
    fixed.check <- rbind(fixed.check, cbind(data.frame(Year = Year), 
                                             as.data.frame(as.list(sapply(changes, median))),
                                             data.frame(Bias = median(error),
                                                        AbsError = median(abs(error)),
                                                        RMSE = sqrt(mean(error^2)))))
    
    data_temp <- data.frame(Year = Year, Bias_proj = median(error.proj), Bias_LTRE = median(error.LTRE),
                              RMSE_proj = sqrt(mean(error.proj^2)), RMSE_LTRE = sqrt(mean(error.LTRE^2)))
    if(Immigration == "perRecruit"){
      data_temp$Bias_parameterization <- median(errors$Parameterization)
      data_temp$RMSE_parameterization <- sqrt(mean(errors$Parameterization^2))
    }
    error.check <- rbind(error.check, data_temp)
    
    change.summary <- rbind(change.summary, summarize(changes, Year))
    error.summary <- rbind(error.summary, summarize(errors, Year))
  }
  
  ## Optional: plot agreement of year-specific median changes in lambda
  file.suffix <- ifelse(Immigration == "perRecruit", "", paste0("_", Immigration))
  if(plot){
    if(!dir.exists("Plots")){dir.create("Plots")}
    pdf(paste0("Plots/FixedLTRE_check", file.suffix, ".pdf"), width = 10, height = 5)
    par(mfrow = c(1, 2))
    lim <- range(c(fixed.check$Realized, fixed.check$Explained))
    graphics::plot(fixed.check$Realized, fixed.check$Explained, xlim = lim, ylim = lim,
         xlab = "Realized change in population growth", ylab = "Sum of LTRE contributions",
         asp = 1, pch = 16)
    abline(0, 1, col = "red")
    text(fixed.check$Realized, fixed.check$Explained, labels = fixed.check$Year, pos = 3, cex = 0.7)
    
    projected <- if(Immigration == "perRecruit"){fixed.check$Projected_LTRE}else{fixed.check$Projected}
    lim <- range(c(projected, fixed.check$Explained))
    graphics::plot(projected, fixed.check$Explained, xlim = lim, ylim = lim,
         xlab = "Projected change in population growth", ylab = "Sum of LTRE contributions",
         asp = 1, pch = 16)
    abline(0, 1, col = "red")
    text(projected, fixed.check$Explained, labels = fixed.check$Year, pos = 3, cex = 0.7)
    dev.off()
  }
  
  ## Save (optional) and return results
  if(save){
    write.csv(fixed.check, paste0("FixedLTRE_check_changes", file.suffix, ".csv"), row.names = FALSE)
    write.csv(error.check, paste0("FixedLTRE_check_errors", file.suffix, ".csv"), row.names = FALSE)
    write.csv(change.summary, paste0("FixedLTRE_check_changes_summary", file.suffix, ".csv"), row.names = FALSE)
    write.csv(error.summary, paste0("FixedLTRE_check_errors_summary", file.suffix, ".csv"), row.names = FALSE)
  }
  
  results <- list(fixed.check = fixed.check, error.check = error.check,
                   change.summary = change.summary, error.summary = error.summary,
                   Immigration = Immigration)
  return(results)
}
